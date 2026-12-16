#!/usr/bin/env python3
"""Figure 6 / 04: desmoplastic margin fraction (panel E; Margin_myCAF / (Margin_myCAF + Stroma_myCAF) cells, >= 20 in each) and cancer-myCAF_ACTA2
proximity within Margin_myCAF (panel F; 00_config.cpscore, >= 20 cells of each type); patient = mean over specimens; N0 vs N+ Mann-Whitney, Spearman with nodes.
work/Figure6/_data/specimens.tsv, cells, niches -> work/Figure6/_data/{desmo_fraction, desmo_fraction_stats, proximity, proximity_stats}.tsv
"""
import os, numpy as np, pandas as pd
from importlib.machinery import SourceFileLoader
from scipy import stats
cfg = SourceFileLoader('cfg', os.path.join(os.path.dirname(os.path.abspath(__file__)), '00_config.py')).load_module()
S = cfg.specimens(); B, Cn = [], []
for coh in ['discovery', 'validation']:
    C = cfg.load_cells(coh)
    n = C.groupby(['sample_id', 'niche']).size().unstack(fill_value=0)
    for s, r in n.iterrows():
        m, st = r.get('Margin_myCAF', 0), r.get('Stroma_myCAF', 0)
        if m >= 20 and st >= 20: B.append(dict(sample_id=s, v=m / (m + st)))
    for s, c in C[C.niche == 'Margin_myCAF'].groupby('sample_id'):
        ct = c.celltype2.values
        if (ct == 'Cancer').sum() < 20 or (ct == 'myCAF_ACTA2').sum() < 20: continue
        Cn.append(dict(sample_id=s, v=cfg.cpscore(c[['x_coord', 'y_coord']].values, ct)))
def patient(rows):
    d = pd.DataFrame(rows).merge(S, on='sample_id')
    return d.groupby(['patient_id', 'cohort', 'whole']).agg(v=('v', 'mean'), Npos=('Npos', 'first'), nodes=('n_pos_nodes', 'first')).reset_index()
def test(P):
    R = []
    for coh, e in P.groupby('cohort'):
        x = e.v; r = cfg.mw(x, e.Npos); rho = stats.spearmanr(x, e.nodes, nan_policy='omit')
        R.append(dict(cohort=coh, n_N0=r['n0'], n_Npos=r['n1'], med_N0=e.v[e.Npos == 0].median(), med_Npos=e.v[e.Npos == 1].median(), AUC=r['AUC'], P=r['P'], rho_nodes=rho.correlation, P_nodes=rho.pvalue))
    return pd.DataFrame(R)
for name, rows in [('desmo_fraction', B), ('proximity', Cn)]:
    P = patient(rows); P.to_csv(f'{cfg.D}/{name}.tsv', sep='\t', index=False); R = test(P); R.to_csv(f'{cfg.D}/{name}_stats.tsv', sep='\t', index=False)
