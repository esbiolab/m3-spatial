#!/usr/bin/env python3
"""Figure 6 / 06: Mph_SPP1 abundance (proportion of Mph_SPP1 among nonmalignant cells of the specimen, patient mean) vs cancer-cell hypoxia (panel C)
and vs the desmoplastic margin fraction (panel D); Spearman per cohort.
work/Figure6/_data/{specimens, hypoxia, desmo_fraction}.tsv, cells -> work/Figure6/_data/{spp1_abundance, spp1_abundance_stats}.tsv
"""
import os, pandas as pd
from importlib.machinery import SourceFileLoader
from scipy import stats
cfg = SourceFileLoader('cfg', os.path.join(os.path.dirname(os.path.abspath(__file__)), '00_config.py')).load_module()
S = cfg.specimens(); rows = []
for coh in ['discovery', 'validation']:
    C = cfg.load_cells(coh)
    for s, c in C.groupby('sample_id'):
        t = c.celltype2.astype(str); rows.append(dict(sample_id=s, cohort=coh, spp1=(t == 'Mph_SPP1').sum() / max((t != 'Cancer').sum(), 1)))
A = pd.DataFrame(rows).merge(S[['sample_id', 'patient_id']], on='sample_id').groupby(['patient_id', 'cohort']).spp1.mean().reset_index()
H = pd.read_csv(f'{cfg.D}/hypoxia.tsv', sep='\t')[['patient_id', 'Npos', 'v']].rename(columns={'v': 'hypoxia'})
B = pd.read_csv(f'{cfg.D}/desmo_fraction.tsv', sep='\t')[['patient_id', 'v']].rename(columns={'v': 'desmo'})
A = A.merge(H, on='patient_id', how='left').merge(B, on='patient_id', how='left'); A.to_csv(f'{cfg.D}/spp1_abundance.tsv', sep='\t', index=False)
st = []
for coh, e in A.groupby('cohort'):
    for y in ['hypoxia', 'desmo']:
        q = e[['spp1', y]].dropna(); r = stats.spearmanr(q.spp1, q[y]); st.append(dict(cohort=coh, y=y, n=len(q), rho=r[0], P=r[1]))
st = pd.DataFrame(st); st.to_csv(f'{cfg.D}/spp1_abundance_stats.tsv', sep='\t', index=False)
